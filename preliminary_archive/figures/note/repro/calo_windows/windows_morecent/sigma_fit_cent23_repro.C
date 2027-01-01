#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent23()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.985847,227.8704,22.58647);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_sigma_cent23_fx1024[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent23_fy1024[8] = { 1, 2.167701, 4.00468, 6.70927, 9.497259, 12.23286, 14.77543, 16.35219 };
   Double_t g_sigma_cent23_fex1024[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent23_fey1024[8] = { 0.001008452, 0.00226757, 0.004465682, 0.008388795, 0.01351876, 0.01984479, 0.02674292, 0.03213135 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent23_fx1024,g_sigma_cent23_fy1024,g_sigma_cent23_fex1024,g_sigma_cent23_fey1024);
   gre->SetName("g_sigma_cent23");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent231024 = new TH1F("Graph_g_sigma_cent231024","Graph",100,0,185.8);
   Graph_g_sigma_cent231024->SetMinimum(0);
   Graph_g_sigma_cent231024->SetMaximum(21.25785);
   Graph_g_sigma_cent231024->SetDirectory(nullptr);
   Graph_g_sigma_cent231024->SetStats(0);
   Graph_g_sigma_cent231024->SetLineWidth(2);
   Graph_g_sigma_cent231024->SetMarkerStyle(20);
   Graph_g_sigma_cent231024->SetMarkerSize(1.2);
   Graph_g_sigma_cent231024->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent231024->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent231024->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent231024->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent231024->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent231024->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent231024->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent231024->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent231024->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent231024->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent231024->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent231024->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent231024->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent231024->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent231024->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent231024->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent231024->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent231024->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent231024->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent231024->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent231024);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma24 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma24->SetFillColor(19);
   fit_sigma24->SetFillStyle(0);
   fit_sigma24->SetMarkerStyle(20);
   fit_sigma24->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma24->SetLineColor(ci);
   fit_sigma24->SetLineStyle(2);
   fit_sigma24->SetLineWidth(2);
   fit_sigma24->GetXaxis()->SetLabelFont(42);
   fit_sigma24->GetXaxis()->SetLabelSize(0.05);
   fit_sigma24->GetXaxis()->SetTitleSize(0.05);
   fit_sigma24->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma24->GetXaxis()->SetTitleFont(42);
   fit_sigma24->GetYaxis()->SetLabelFont(42);
   fit_sigma24->GetYaxis()->SetLabelSize(0.05);
   fit_sigma24->GetYaxis()->SetTitleSize(0.05);
   fit_sigma24->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma24->GetYaxis()->SetTitleFont(42);
   fit_sigma24->SetParameter(0,0.5549514);
   fit_sigma24->SetParError(0,0);
   fit_sigma24->SetParLimits(0,0,0);
   fit_sigma24->Draw("SAME");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.79,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.73,"46-48% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.55");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
