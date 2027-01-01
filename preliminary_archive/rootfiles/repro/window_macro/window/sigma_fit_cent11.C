#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent11()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.486118,227.8704,25.42133);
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
   
   Double_t g_sigma_cent11_fx1012[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent11_fy1012[8] = { 1, 2.200584, 4.140547, 7.101737, 10.2671, 13.4596, 16.4991, 18.40458 };
   Double_t g_sigma_cent11_fex1012[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent11_fey1012[8] = { 0.0007243035, 0.001664818, 0.003458692, 0.007117671, 0.01243919, 0.01939937, 0.02716132, 0.03330228 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent11_fx1012,g_sigma_cent11_fy1012,g_sigma_cent11_fex1012,g_sigma_cent11_fey1012);
   gre->SetName("g_sigma_cent11");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent111012 = new TH1F("Graph_g_sigma_cent111012","Graph",100,0,185.8);
   Graph_g_sigma_cent111012->SetMinimum(0);
   Graph_g_sigma_cent111012->SetMaximum(23.92596);
   Graph_g_sigma_cent111012->SetDirectory(nullptr);
   Graph_g_sigma_cent111012->SetStats(0);
   Graph_g_sigma_cent111012->SetLineWidth(2);
   Graph_g_sigma_cent111012->SetMarkerStyle(20);
   Graph_g_sigma_cent111012->SetMarkerSize(1.2);
   Graph_g_sigma_cent111012->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent111012->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent111012->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent111012->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent111012->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent111012->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent111012->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent111012->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent111012->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent111012->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent111012->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent111012->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent111012->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent111012->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent111012->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent111012->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent111012->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent111012->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent111012->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent111012->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent111012);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma12 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma12->SetFillColor(19);
   fit_sigma12->SetFillStyle(0);
   fit_sigma12->SetMarkerStyle(20);
   fit_sigma12->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma12->SetLineColor(ci);
   fit_sigma12->SetLineStyle(2);
   fit_sigma12->SetLineWidth(2);
   fit_sigma12->GetXaxis()->SetLabelFont(42);
   fit_sigma12->GetXaxis()->SetLabelSize(0.05);
   fit_sigma12->GetXaxis()->SetTitleSize(0.05);
   fit_sigma12->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma12->GetXaxis()->SetTitleFont(42);
   fit_sigma12->GetYaxis()->SetLabelFont(42);
   fit_sigma12->GetYaxis()->SetLabelSize(0.05);
   fit_sigma12->GetYaxis()->SetTitleSize(0.05);
   fit_sigma12->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma12->GetYaxis()->SetTitleFont(42);
   fit_sigma12->SetParameter(0,0.5743772);
   fit_sigma12->SetParError(0,0);
   fit_sigma12->SetParLimits(0,0,0);
   fit_sigma12->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"22-24% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.57");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
