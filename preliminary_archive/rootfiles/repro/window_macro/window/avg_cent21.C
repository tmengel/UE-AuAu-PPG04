#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent21()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-6.799938,227.8704,38.53298);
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
   
   Double_t g_avg_et_cent21_fx1062[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent21_fy1062[8] = { 0.170747, 0.6742512, 2.007689, 4.987006, 9.263426, 14.84622, 21.77073, 27.89718 };
   Double_t g_avg_et_cent21_fex1062[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent21_fey1062[8] = { 0.000214797, 0.000855089, 0.002569991, 0.006452661, 0.01212888, 0.01967758, 0.02900541, 0.03741348 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent21_fx1062,g_avg_et_cent21_fy1062,g_avg_et_cent21_fex1062,g_avg_et_cent21_fey1062);
   gre->SetName("g_avg_et_cent21");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent211062 = new TH1F("Graph_g_avg_et_cent211062","Graph",100,0,185.8);
   Graph_g_avg_et_cent211062->SetMinimum(0);
   Graph_g_avg_et_cent211062->SetMaximum(36.26633);
   Graph_g_avg_et_cent211062->SetDirectory(nullptr);
   Graph_g_avg_et_cent211062->SetStats(0);
   Graph_g_avg_et_cent211062->SetLineWidth(2);
   Graph_g_avg_et_cent211062->SetMarkerStyle(20);
   Graph_g_avg_et_cent211062->SetMarkerSize(1.2);
   Graph_g_avg_et_cent211062->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent211062->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent211062->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent211062->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent211062->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent211062->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent211062->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent211062->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent211062->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent211062->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent211062->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent211062->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent211062->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent211062->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent211062->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent211062->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent211062->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent211062->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent211062->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent211062->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent211062);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"42-44%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
