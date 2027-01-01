#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent21()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.085502,227.8704,23.15118);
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
   
   Double_t g_sigma_cent21_fx1022[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent21_fy1022[8] = { 1, 2.175067, 4.034806, 6.795502, 9.662044, 12.48557, 15.12086, 16.76103 };
   Double_t g_sigma_cent21_fex1022[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent21_fey1022[8] = { 0.0009577832, 0.002164824, 0.004312923, 0.008229209, 0.01344288, 0.01993477, 0.02702082, 0.03254193 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent21_fx1022,g_sigma_cent21_fy1022,g_sigma_cent21_fex1022,g_sigma_cent21_fey1022);
   gre->SetName("g_sigma_cent21");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent211022 = new TH1F("Graph_g_sigma_cent211022","Graph",100,0,185.8);
   Graph_g_sigma_cent211022->SetMinimum(0);
   Graph_g_sigma_cent211022->SetMaximum(21.78934);
   Graph_g_sigma_cent211022->SetDirectory(nullptr);
   Graph_g_sigma_cent211022->SetStats(0);
   Graph_g_sigma_cent211022->SetLineWidth(2);
   Graph_g_sigma_cent211022->SetMarkerStyle(20);
   Graph_g_sigma_cent211022->SetMarkerSize(1.2);
   Graph_g_sigma_cent211022->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent211022->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent211022->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent211022->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent211022->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent211022->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent211022->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent211022->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent211022->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent211022->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent211022->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent211022->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent211022->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent211022->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent211022->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent211022->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent211022->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent211022->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent211022->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent211022->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent211022);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma22 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma22->SetFillColor(19);
   fit_sigma22->SetFillStyle(0);
   fit_sigma22->SetMarkerStyle(20);
   fit_sigma22->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma22->SetLineColor(ci);
   fit_sigma22->SetLineStyle(2);
   fit_sigma22->SetLineWidth(2);
   fit_sigma22->GetXaxis()->SetLabelFont(42);
   fit_sigma22->GetXaxis()->SetLabelSize(0.05);
   fit_sigma22->GetXaxis()->SetTitleSize(0.05);
   fit_sigma22->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma22->GetXaxis()->SetTitleFont(42);
   fit_sigma22->GetYaxis()->SetLabelFont(42);
   fit_sigma22->GetYaxis()->SetLabelSize(0.05);
   fit_sigma22->GetYaxis()->SetTitleSize(0.05);
   fit_sigma22->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma22->GetYaxis()->SetTitleFont(42);
   fit_sigma22->SetParameter(0,0.559219);
   fit_sigma22->SetParError(0,0);
   fit_sigma22->SetParLimits(0,0,0);
   fit_sigma22->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"42-44% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.56");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
