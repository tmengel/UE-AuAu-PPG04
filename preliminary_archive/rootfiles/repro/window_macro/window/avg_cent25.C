#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent25()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.47638,227.8704,25.36615);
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
   
   Double_t g_avg_et_cent25_fx1066[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent25_fy1066[8] = { 0.1126752, 0.4446523, 1.323013, 3.285069, 6.100274, 9.770356, 14.3286, 18.36464 };
   Double_t g_avg_et_cent25_fex1066[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent25_fey1066[8] = { 0.0001705677, 0.0006791379, 0.002040247, 0.005118951, 0.009633866, 0.01559476, 0.02300948, 0.02971747 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent25_fx1066,g_avg_et_cent25_fy1066,g_avg_et_cent25_fex1066,g_avg_et_cent25_fey1066);
   gre->SetName("g_avg_et_cent25");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent251066 = new TH1F("Graph_g_avg_et_cent251066","Graph",100,0,185.8);
   Graph_g_avg_et_cent251066->SetMinimum(0);
   Graph_g_avg_et_cent251066->SetMaximum(23.87403);
   Graph_g_avg_et_cent251066->SetDirectory(nullptr);
   Graph_g_avg_et_cent251066->SetStats(0);
   Graph_g_avg_et_cent251066->SetLineWidth(2);
   Graph_g_avg_et_cent251066->SetMarkerStyle(20);
   Graph_g_avg_et_cent251066->SetMarkerSize(1.2);
   Graph_g_avg_et_cent251066->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent251066->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent251066->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent251066->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent251066->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent251066->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent251066->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent251066->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent251066->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent251066->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent251066->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent251066->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent251066->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent251066->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent251066->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent251066->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent251066->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent251066->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent251066->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent251066->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent251066);
   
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
      tex = new TLatex(0.19,0.75,"50-52%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
